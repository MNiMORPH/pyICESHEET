"""Build the conditioned Greenland fields (bed, shear stress, observed surface).

The canonical reconstruction is ``python -m pyicesheet greenland.yml``. This script
produces the *auxiliary* ``greenland_fields.npz`` that the calibration
(``calibrate_tau.py``) and Fortran-comparison (``make_fortran_reference.py``)
workflows consume: the bed, the basal shear stress, and the observed BedMachine
surface, all area-averaged to the model resolution and conditioned exactly as the
solver sees them. It stays a separate step because the config runner does not read
the observed surface (only bed / tau / margin).

Resolution is given in metres and snapped to an integer multiple of the DEM's
native resolution — the same rule the run config uses — and the reads are always
area-averaged (never strided). Arrays are saved north-first (``yb`` descending),
as the consumers expect.

Usage:
    python build_fields.py [--resolution 5000] [--out greenland_fields.npz]
"""

from __future__ import annotations

import argparse

import numpy as np
from scipy.ndimage import gaussian_filter

from pyicesheet.io.raster import read_netcdf_coarsened, fill_invalid
from pyicesheet.io.vector import read_polygons, rasterize_polygons
from pyicesheet.run import _native_resolution, _factor

from _paths import BED, SHEAR_STRESS


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", default=BED, help="BedMachine bed DEM (NetCDF)")
    ap.add_argument("--shear-stress", default=SHEAR_STRESS,
                    help="basal shear-stress polygons (attribute 'shear_stre', Pa)")
    ap.add_argument("--resolution", type=float, default=5000.0,
                    help="target model-grid resolution [m] (snapped to native)")
    ap.add_argument("--out", default="greenland_fields.npz")
    args = ap.parse_args()

    native = _native_resolution(args.bed)
    factor = _factor(args.resolution, native, snap=True)
    resolution = factor * native
    sigma = 1.0                    # smooth_length = resolution -> 1 cell (matches the runner)

    # Area-average bed + observed surface to the grid (yb descending / north-first).
    xb, yb, bed = read_netcdf_coarsened(args.bed, "bed", factor=factor)
    _, _, obs = read_netcdf_coarsened(args.bed, "surface", factor=factor)
    bed = gaussian_filter(fill_invalid(bed, "nearest"), sigma)
    obs = fill_invalid(obs, "nearest")            # observed target: not smoothed

    ss = read_polygons(args.shear_stress)
    tau = rasterize_polygons(ss.geometry, ss["shear_stre"], xb, yb, fill=np.nan)
    tau = gaussian_filter(fill_invalid(tau, "nearest"), sigma)

    np.savez(args.out, xb=xb, yb=yb, bed=bed, tau=tau, surf_obs=obs)
    print(f"wrote {args.out}: grid {bed.shape} at {int(resolution)} m "
          f"(factor {factor} x {int(native)} m native)")


if __name__ == "__main__":
    main()
