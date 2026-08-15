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
    return bed, tau, margin


def test_run_grid_is_the_default():
    bed, tau, margin = _fields()
    surf = run({"inputs": {"bed": bed, "tau": tau, "margin": margin},
                "config": {"min_thickness": 1.0}})
    assert isinstance(surf, GridSurface)
    assert np.nanmax(surf.thickness) > 1500.0


def test_run_flowline_method():
    bed, tau, margin = _fields()
    surf = run({"method": "flowline",
                "inputs": {"bed": bed, "tau": tau, "margin": margin},
                "config": {"spacing": 15000.0, "elevation_interval": 200.0,
                           "max_elevation": 5000.0}})
    assert isinstance(surf, IceSurface)
    assert np.nanmax(surf.thickness) > 1500.0


def test_run_unknown_method_raises():
    bed, tau, margin = _fields()
    with pytest.raises(ValueError):
        run({"method": "bogus", "inputs": {"bed": bed, "tau": tau, "margin": margin}})


def test_run_writes_npz_grid(tmp_path):
    bed, tau, margin = _fields()
    out = tmp_path / "recon.npz"
    run({"inputs": {"bed": bed, "tau": tau, "margin": margin},
         "output": {"path": str(out)}})
    d = np.load(out)
    assert {"x", "y", "elevation", "thickness", "bed"} <= set(d.files)
    assert d["elevation"].ndim == 2


def test_load_config_yaml(tmp_path):
    pytest.importorskip("yaml")
    p = tmp_path / "c.yml"
    p.write_text("method: grid\ninputs: {}\n")
    cfg = load_config(str(p))
    assert cfg["method"] == "grid"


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

    tau = _tau_field({"polygons": str(shp), "attribute": "value"}, bed)
    # RasterField is ascending-y: row 0 = south (y<0), last row = north (y>0).
    assert tau.values[-1, 40] == pytest.approx(2.0e5)   # north half
    assert tau.values[0, 40] == pytest.approx(1.0e5)    # south half
