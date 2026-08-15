"""Reconstruct the Greenland ice sheet with pyICESHEET (fast grid solver).

Inputs (see README.md for provenance):
  * bed topography   : BedMachineGreenland-v6.nc  (NSIDC; EPSG:3413, 150 m)
  * ice margin       : outline5.shp               (from the ICESHEET repo)
  * basal shear stress: shear_stress.shp          (polygons, Pa; ICESHEET repo)

All three are in the same NSIDC polar-stereographic CRS (EPSG:3413), so no
reprojection is needed — coordinates are metres throughout.

This uses the Eulerian grid (eikonal) solver (Design Note 05): it solves the
perfectly-plastic stress balance directly on the raster, forms ice divides
automatically where fronts meet, and reconstructs Greenland in ~1 s — ~300x
faster than the flowline solver, closer to the observed surface, and the same
raster-in/raster-out path the GRASS addon targets.

The shear-stress polygons are rasterized and then *smoothed* (a Gaussian filter):
smoothing is a deliberate upstream operator, kept out of the solver, because the
solver assumes it is handed a smooth, sampleable field.

Usage:
    python run_greenland.py [--bed PATH] [--resolution-factor N]
    python run_greenland.py --save-fields greenland_fields.npz   # for calibrate/Fortran
"""

from __future__ import annotations

import argparse
import time

import numpy as np
from scipy.ndimage import gaussian_filter

from pyicesheet import GridConfig, GridModel, RasterField
from pyicesheet.io.raster import (read_netcdf_downsampled, read_netcdf_coarsened,
                                  fill_invalid)
from pyicesheet.io.vector import read_polygon, read_polygons, rasterize_polygons

from _paths import BED, SHEAR_STRESS, MARGIN


def build_fields(bed_path, ss_path, factor, tau_sigma=1.5, bed_sigma=1.0,
                 reduce="stride"):
    """Load bed, observed surface, and shear stress onto a common grid.

    Returns ``(xb, yb, bed, tau, obs)`` in the native BedMachine orientation
    (``xb`` ascending, ``yb`` descending — so row 0 is north). Smoothing of tau
    and bed is applied here as an explicit upstream operator; the observed surface
    is passed through unsmoothed (it is only a comparison / calibration
    reference). ``main`` feeds the ascending-y flip of these to the grid solver.

    ``reduce`` chooses how the 150 m bed/surface are brought to the coarse grid:
    ``"stride"`` point-samples every ``factor`` cells (fast; fine for a quick
    reconstruction), ``"mean"`` area-averages ``factor x factor`` blocks (the
    physically correct reduction — a coarse cell is the mean of the fine cells it
    covers — for fair coarse-vs-observed statistics and calibration; costs a full
    read of the multi-GB DEM).
    """
    read = read_netcdf_coarsened if reduce == "mean" else read_netcdf_downsampled
    xb, yb, bed = read(bed_path, "bed", factor=factor)
    bed = fill_invalid(bed, method="nearest")
    _, _, obs = read(bed_path, "surface", factor=factor)
    obs = fill_invalid(obs, method="nearest")

    ss = read_polygons(ss_path)
    tau = rasterize_polygons(ss.geometry, ss["shear_stre"], xb, yb, fill=np.nan)
    tau = fill_invalid(tau, method="nearest")

    tau = gaussian_filter(tau, sigma=tau_sigma)
    bed = gaussian_filter(bed, sigma=bed_sigma)
    return xb, yb, bed, tau, obs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", default=BED, help="BedMachine bed DEM (NetCDF)")
    ap.add_argument("--shear-stress", default=SHEAR_STRESS,
                    help="basal shear-stress polygons (attribute 'shear_stre', Pa)")
    ap.add_argument("--margin", default=MARGIN, help="ice-margin polygon (vector)")
    ap.add_argument("--resolution-factor", type=int, default=33,
                    help="downsample factor from the 150 m bed (33 ~ 5 km)")
    ap.add_argument("--reduce", choices=("stride", "mean"), default="stride",
                    help="how to bring the 150 m bed/surface to the coarse grid: "
                         "'stride' (fast point-sample) or 'mean' (area-average, "
                         "correct for coarse-vs-observed stats / calibration; "
                         "costs a full read of the DEM)")
    ap.add_argument("--simplify", type=float, default=None,
                    help="margin simplification tolerance [m]; default one grid "
                         "cell. Greenland's mapped margin has ~35k fjord-scale "
                         "vertices, far finer than a coarse grid resolves.")
    ap.add_argument("--min-thickness", type=float, default=1.0)
    ap.add_argument("--tau-sigma", type=float, default=1.5)
    ap.add_argument("--bed-sigma", type=float, default=1.0)
    ap.add_argument("--out", default="greenland_recon.npz")
    ap.add_argument("--save-fields", default=None,
                    help="also write the conditioned fields (xb, yb, bed, tau, "
                         "surf_obs) here, for calibrate_tau.py and "
                         "make_fortran_reference.py")
    args = ap.parse_args()

    xb, yb, bed, tau, obs = build_fields(
        args.bed, args.shear_stress, args.resolution_factor,
        args.tau_sigma, args.bed_sigma, reduce=args.reduce)
    dx = abs(xb[1] - xb[0])

    if args.save_fields:
        # Native north-first orientation (yb descending), as the consumers expect.
        np.savez(args.save_fields, xb=xb, yb=yb, bed=bed, tau=tau, surf_obs=obs)
        print(f"wrote {args.save_fields} (conditioned fields for "
              f"calibration / Fortran reference)")

    margin = read_polygon(args.margin)
    tol = args.simplify if args.simplify is not None else dx
    if tol > 0:
        v0 = len(margin.exterior.coords)
        margin = margin.simplify(tol)
        print(f"margin simplified: {v0} -> {len(margin.exterior.coords)} vertices "
              f"(tol {tol:.0f} m)")

    # RasterField.from_arrays flips the native north-first arrays to ascending y.
    bed_f = RasterField.from_arrays(xb, yb, bed)
    tau_f = RasterField.from_arrays(xb, yb, tau)

    cfg = GridConfig(min_thickness=args.min_thickness, min_elevation=0.0)
    t0 = time.time()
    surf = GridModel(bed_f, tau_f, margin, cfg).solve()
    print(f"solve: {time.time() - t0:.2f} s ({surf.iterations} sweeps), "
          f"grid {bed.shape} at {int(dx)} m, "
          f"max surface {np.nanmax(surf.surface):.0f} m")

    np.savez(args.out, x=surf.x, y=surf.y, elevation=surf.surface,
             thickness=surf.thickness, bed=surf.bed)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
