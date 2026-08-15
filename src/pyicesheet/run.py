"""Run a reconstruction from a declarative config (a dict or a YAML file).

This is the declarative counterpart to building :class:`~pyicesheet.grid.GridModel`
/ :class:`~pyicesheet.solver.FlowlineModel` by hand: pick a solver, describe the
inputs in metres, solve, and (optionally) write the surface. It is the convenient
entry point for batch / HPC runs and a GRASS-adjacent workflow.

Schema (paths absolute or relative to the working directory)::

    solver: grid                 # bare string, or a block to tune:
    # solver: {name: grid, tol: 0.01}

    grid:
      resolution: 5000           # target model-grid resolution, metres
      snap: true                 # snap to the nearest integer multiple of the
                                 # source's native resolution (no interpolation)

    inputs:
      bed_elevation:      {path: bed.nc, variable: bed}
      basal_shear_stress: {path: tau.shp, attribute: shear_stre}   # polygons
      # basal_shear_stress: {path: tau.nc, variable: tau}          # ...or a raster
      ice_margin:         {path: margin.shp}

    output: {path: out.tif}      # .tif (GeoTIFF) | .npz

Rasters are always **area-averaged** to the grid resolution (never strided). Two
length scales default to the grid resolution and need setting only to override:
``smooth_length`` (Gaussian smoothing of a field, metres) on ``bed_elevation`` /
``basal_shear_stress``, and ``simplify`` (margin tolerance, metres) on
``ice_margin``. ``variable`` is needed only for multi-layer sources (e.g.
BedMachine). Any field may instead be an in-memory object — a
:class:`~pyicesheet.fields.RasterField` for the rasters, a shapely geometry for
the margin — for programmatic use.

Run from the command line with ``python -m pyicesheet CONFIG.yml``.
"""

from __future__ import annotations

import numpy as np

from .config import GridConfig, FlowlineConfig
from .fields import RasterField

__all__ = ["load_config", "build_model", "run"]


def load_config(config):
    """Return a config dict from a dict (passthrough) or a YAML file path."""
    if isinstance(config, dict):
        return config
    import yaml
    with open(config) as fh:
        return yaml.safe_load(fh)


def _solver_spec(cfg):
    """(name, params) from ``solver: grid`` or ``solver: {name: grid, ...}``."""
    s = cfg.get("solver", "grid")
    if isinstance(s, str):
        return s, {}
    params = dict(s)
    return params.pop("name", "grid"), params


def _native_resolution(path, coord="x"):
    """Native cell size of a NetCDF grid (metres), from its coordinate spacing."""
    import netCDF4
    ds = netCDF4.Dataset(path)
    try:
        c = np.asarray(ds[coord][:2], dtype=float)
    finally:
        ds.close()
    return abs(float(c[1] - c[0]))


def _factor(target_resolution, native, snap):
    """Integer downsample factor to reach (a snap of) the target resolution."""
    if not snap:
        raise NotImplementedError(
            "snap: false (exact resampling) is not implemented; use snap: true")
    return max(1, int(round(float(target_resolution) / native)))


def _netcdf_variable(path, variable):
    """The data variable to read: the given name, or the sole non-coordinate one."""
    if variable is not None:
        return variable
    import netCDF4
    ds = netCDF4.Dataset(path)
    try:
        coords = set(ds.dimensions)
        data = [v for v in ds.variables if v not in coords]
    finally:
        ds.close()
    if len(data) == 1:
        return data[0]
    raise ValueError(
        f"{path}: several variables {data}; specify one with `variable:`")


def _smooth(values, length, resolution):
    """Gaussian-smooth by a physical ``length`` (metres); sigma = length / res."""
    length = resolution if length is None else float(length)
    sigma = length / resolution
    if sigma <= 0.0:
        return values
    from scipy.ndimage import gaussian_filter
    return gaussian_filter(values, sigma)


def _read_raster_field(spec, factor, resolution):
    """Read a NetCDF raster, area-average to the grid, smooth, -> RasterField."""
    from .io.raster import read_netcdf_coarsened, fill_invalid
    var = _netcdf_variable(spec["path"], spec.get("variable"))
    x, y, v = read_netcdf_coarsened(spec["path"], var, factor=factor)
    v = _smooth(fill_invalid(v, "nearest"), spec.get("smooth_length"), resolution)
    return RasterField.from_arrays(x, y, v)


def _bed_field(spec, grid):
    """Build the bed field and return (field, actual_resolution)."""
    if isinstance(spec, RasterField):
        return spec, abs(float(spec.x[1] - spec.x[0]))
    target = float(grid["resolution"])
    native = _native_resolution(spec["path"])
    factor = _factor(target, native, grid.get("snap", True))
    resolution = factor * native
    return _read_raster_field(spec, factor, resolution), resolution


def _tau_field(spec, bed, resolution):
    """Shear-stress field on the bed grid: polygons (attribute) or raster (variable)."""
    if isinstance(spec, RasterField):
        return spec
    if "attribute" in spec:                       # polygon shear stress
        from .io.vector import read_polygons, rasterize_polygons
        from .io.raster import fill_invalid
        ss = read_polygons(spec["path"])
        # rasterize_polygons is north-first; RasterField wants ascending y -> flip.
        tau = rasterize_polygons(ss.geometry, ss[spec["attribute"]],
                                 bed.x, bed.y, fill=np.nan)
        tau = _smooth(fill_invalid(tau, "nearest"),
                      spec.get("smooth_length"), resolution)
        return RasterField(bed.x, bed.y, tau[::-1, :])
    native = _native_resolution(spec["path"])     # raster shear stress
    field = _read_raster_field(spec, _factor(resolution, native, True), resolution)
    if field.values.shape != bed.values.shape:
        raise ValueError(
            f"shear-stress grid {field.values.shape} != bed grid "
            f"{bed.values.shape}; give it as polygons or on the bed's grid")
    return field


def _margin(spec, resolution):
    """Return (margin geometry, CRS). CRS is None for an in-memory geometry."""
    from shapely.geometry.base import BaseGeometry
    if isinstance(spec, BaseGeometry):
        return spec, None
    from .io.vector import read_polygons
    gdf = read_polygons(spec["path"])
    poly, crs = gdf.geometry.iloc[0], gdf.crs
    tol = float(spec.get("simplify", resolution))   # defaults to the grid resolution
    return (poly.simplify(tol) if tol > 0 else poly), crs


def _write_output(surface, spec, crs=None):
    """Write a GridSurface/IceSurface to .tif (GeoTIFF, with CRS) or .npz."""
    path = spec["path"]
    crs = spec.get("crs", crs)                    # explicit config override wins
    grid = hasattr(surface, "surface")            # GridSurface vs IceSurface cloud
    if path.endswith((".tif", ".tiff")):
        if not grid:
            raise ValueError("GeoTIFF output requires the grid solver")
        from .io.raster import write_geotiff
        write_geotiff(path, surface.surface[::-1, :], surface.x, surface.y, crs=crs)
    elif path.endswith(".npz"):
        elev = surface.surface if grid else surface.elevation
        np.savez(path, x=surface.x, y=surface.y, elevation=elev,
                 thickness=surface.thickness, bed=surface.bed)
    else:
        raise ValueError(f"unknown output extension: {path!r} (use .tif or .npz)")


def build_model(config):
    """Build the (unsolved) solver from a config; return (model, resolution, crs).

    Shared by :func:`run` and the BMI adapter so there is one config vocabulary and
    one (area-averaging) input path. Call ``.solve()`` on the returned model.
    """
    cfg = load_config(config)
    name, params = _solver_spec(cfg)
    inputs = cfg["inputs"]

    bed, resolution = _bed_field(inputs["bed_elevation"], cfg.get("grid", {}))
    tau = _tau_field(inputs["basal_shear_stress"], bed, resolution)
    margin, crs = _margin(inputs["ice_margin"], resolution)

    if name == "grid":
        from .grid import GridModel
        model = GridModel(bed, tau, margin, GridConfig(**params))
    elif name == "flowline":
        from .solver import FlowlineModel
        model = FlowlineModel(bed, tau, margin, FlowlineConfig(**params))
    else:
        raise ValueError(f"unknown solver {name!r} (use 'grid' or 'flowline')")
    return model, resolution, crs


def run(config):
    """Build inputs, solve, optionally write output; return the surface."""
    cfg = load_config(config)
    model, _, crs = build_model(cfg)
    surface = model.solve()
    if "output" in cfg:
        _write_output(surface, cfg["output"], crs)
    return surface
