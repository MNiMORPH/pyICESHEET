"""Sanity-check a pyICESHEET Greenland reconstruction vs the observed surface.

A perfectly-plastic reconstruction is NOT expected to match the modern observed
ice surface exactly (real ice is not perfectly plastic, and the shear-stress
field is an assumption). This is a *sanity* reference: the reconstruction should
be Greenland-scale ice with a broadly comparable surface. The rigorous validation
is the method-to-method comparison against the original Fortran ICESHEET
(see make_fortran_reference.py).

Usage:
    python compare_observed.py --recon greenland_recon.npz \\
        --bed /path/to/BedMachineGreenland-v6.nc [--figure out.png]
"""

from __future__ import annotations

import argparse

import numpy as np

from pyicesheet import RasterField
from pyicesheet.io.raster import (read_netcdf_downsampled, read_netcdf_coarsened,
                                  fill_invalid)

from _paths import BED


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--recon", default="greenland_recon.npz")
    ap.add_argument("--bed", default=BED)
    ap.add_argument("--factor", type=int, default=33)
    ap.add_argument("--reduce", choices=("stride", "mean"), default="stride",
                    help="reduce the 150 m observed surface by point-sampling "
                         "('stride') or area-averaging ('mean'); 'mean' is the "
                         "fair coarse-vs-observed comparison")
    ap.add_argument("--figure", default=None)
    args = ap.parse_args()

    # Grid reconstruction: x, y are 1-D cell centres, elevation is 2-D (NaN off ice).
    r = np.load(args.recon)
    rx, ry, rE = r["x"], r["y"], r["elevation"]
    XX, YY = np.meshgrid(rx, ry)

    read = read_netcdf_coarsened if args.reduce == "mean" else read_netcdf_downsampled
    xs, ys, obs = read(args.bed, "surface", factor=args.factor)
    obs_f = RasterField.from_arrays(xs, ys, fill_invalid(obs, "nearest"))
    obs_grid = np.asarray(obs_f.value(XX, YY), dtype=float)

    ice = np.isfinite(rE)
    valid = ice & (obs_grid > 1.0)
    resid = rE[valid] - obs_grid[valid]
    print(f"reconstruction: {int(ice.sum())} ice cells, max surface {np.nanmax(rE):.0f} m")
    print(f"observed max surface (over recon ice): {obs_grid[ice].max():.0f} m")
    print(f"residual (recon - observed) over ice, n={int(valid.sum())}:")
    print(f"  mean {resid.mean():+.0f} m   RMS {np.sqrt((resid**2).mean()):.0f} m")
    print(f"  median|.| {np.median(np.abs(resid)):.0f} m   "
          f"p90|.| {np.percentile(np.abs(resid), 90):.0f} m")

    if args.figure:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        extent = [rx.min(), rx.max(), ry.min(), ry.max()]
        diff = np.where(valid, rE - obs_grid, np.nan)
        fig, ax = plt.subplots(1, 2, figsize=(11, 6))
        im = ax[0].imshow(rE, origin="lower", extent=extent, cmap="viridis")
        ax[0].set_title("pyICESHEET reconstructed surface [m]")
        ax[0].set_aspect("equal"); plt.colorbar(im, ax=ax[0], shrink=0.6)
        im2 = ax[1].imshow(diff, origin="lower", extent=extent, cmap="RdBu_r",
                           vmin=-800, vmax=800)
        ax[1].set_title("recon - observed [m]")
        ax[1].set_aspect("equal"); plt.colorbar(im2, ax=ax[1], shrink=0.6)
        fig.tight_layout()
        fig.savefig(args.figure, dpi=120)
        print(f"wrote {args.figure}")


if __name__ == "__main__":
    main()
