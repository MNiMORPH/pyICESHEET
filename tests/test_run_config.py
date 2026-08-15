"""Declarative run config (pyicesheet.run): dispatch, output, tau-from-polygons."""

import numpy as np
import pytest
from shapely.geometry import Point

from pyicesheet import RasterField, run, load_config
from pyicesheet.grid import GridSurface
from pyicesheet.surface import IceSurface


def _fields():
    half, n = 4.0e5, 61
    x = np.linspace(-half, half, n)
    y = np.linspace(-half, half, n)
    XX, _ = np.meshgrid(x, y)
    bed = RasterField(x, y, np.zeros_like(XX))
    tau = RasterField(x, y, np.full_like(XX, 1.0e5))
    margin = Point(0.0, 0.0).buffer(2.0e5, quad_segs=64)
    return {"bed_elevation": bed, "basal_shear_stress": tau, "ice_margin": margin}


def test_run_grid_is_the_default():
    surf = run({"inputs": _fields()})
    assert isinstance(surf, GridSurface)
    assert np.nanmax(surf.thickness) > 1500.0


def test_run_solver_block_tunes_config():
    surf = run({"solver": {"name": "grid", "min_thickness": 1.0, "tol": 0.05},
                "inputs": _fields()})
    assert isinstance(surf, GridSurface)


def test_run_flowline_solver():
    surf = run({"solver": {"name": "flowline", "spacing": 15000.0,
                           "elevation_interval": 200.0, "max_elevation": 5000.0},
                "inputs": _fields()})
    assert isinstance(surf, IceSurface)
    assert np.nanmax(surf.thickness) > 1500.0


def test_run_unknown_solver_raises():
    with pytest.raises(ValueError):
        run({"solver": "bogus", "inputs": _fields()})


def test_run_writes_npz_grid(tmp_path):
    out = tmp_path / "recon.npz"
    run({"inputs": _fields(), "output": {"path": str(out)}})
    d = np.load(out)
    assert {"x", "y", "elevation", "thickness", "bed"} <= set(d.files)
    assert d["elevation"].ndim == 2


def test_load_config_yaml(tmp_path):
    pytest.importorskip("yaml")
    p = tmp_path / "c.yml"
    p.write_text("solver: grid\ninputs: {}\n")
    cfg = load_config(str(p))
    assert cfg["solver"] == "grid"


def test_geotiff_output_carries_crs(tmp_path):
    """The margin's CRS propagates to the GeoTIFF output (not an unprojected raster)."""
    gpd = pytest.importorskip("geopandas")
    rasterio = pytest.importorskip("rasterio")
    import netCDF4
    from shapely.geometry import box

    x = np.arange(0.0, 20000.0, 1000.0)
    y = np.arange(19000.0, -1000.0, -1000.0)            # descending / north-first
    for nm, val in [("bed", 0.0), ("tau", 1.0e5)]:
        ds = netCDF4.Dataset(tmp_path / f"{nm}.nc", "w")
        ds.createDimension("x", len(x)); ds.createDimension("y", len(y))
        ds.createVariable("x", "f8", ("x",))[:] = x
        ds.createVariable("y", "f8", ("y",))[:] = y
        ds.createVariable(nm, "f8", ("y", "x"))[:] = np.full((len(y), len(x)), val)
        ds.close()
    gpd.GeoDataFrame({"i": [0]}, geometry=[box(2000, 2000, 18000, 18000)],
                     crs="EPSG:3413").to_file(tmp_path / "m.shp")

    out = tmp_path / "recon.tif"
    run({"grid": {"resolution": 2000},
         "inputs": {"bed_elevation": {"path": str(tmp_path / "bed.nc"), "variable": "bed"},
                    "basal_shear_stress": {"path": str(tmp_path / "tau.nc"), "variable": "tau"},
                    "ice_margin": {"path": str(tmp_path / "m.shp")}},
         "output": {"path": str(out)}})
    with rasterio.open(out) as ds:
        assert ds.crs is not None and ds.crs.to_epsg() == 3413


def test_tau_from_polygons_orientation(tmp_path):
    """North-value and south-value polygons must land in the right halves.

    Guards the north-first-rasterize -> ascending-y flip. Two polygons cover the
    whole domain with distinct values (a single partial polygon would be smeared
    uniform by the nearest-neighbour gap fill, hiding any flip)."""
    gpd = pytest.importorskip("geopandas")
    from shapely.geometry import box
    from pyicesheet.run import _tau_field

    x = np.linspace(-4e5, 4e5, 81)
    y = np.linspace(-4e5, 4e5, 81)
    bed = RasterField(x, y, np.zeros((81, 81)))
    north = box(-4e5, 0.0, 4e5, 4e5)                 # y > 0
    south = box(-4e5, -4e5, 4e5, 0.0)                # y < 0
    shp = tmp_path / "tau.shp"
    gpd.GeoDataFrame({"value": [2.0e5, 1.0e5]},
                     geometry=[north, south]).to_file(shp)

    tau = _tau_field({"path": str(shp), "attribute": "value", "smooth_length": 0},
                     bed, resolution=1.0e4)
    # RasterField is ascending-y: row 0 = south (y<0), last row = north (y>0).
    assert tau.values[-1, 40] == pytest.approx(2.0e5)   # north half
    assert tau.values[0, 40] == pytest.approx(1.0e5)    # south half
