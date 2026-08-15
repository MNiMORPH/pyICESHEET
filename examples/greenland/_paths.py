"""Input-data locations for the Greenland example.

None of these datasets are redistributed with pyICESHEET (see README.md for
provenance). The defaults point at the maintainer's local copies so the scripts
run with no arguments here; on another machine, override them either with
environment variables or the per-script CLI flags:

  PYICESHEET_BED            BedMachineGreenland-v6.nc (bed DEM; NSIDC, ~2.8 GB)
  PYICESHEET_GREENLAND_DIR  directory holding shear_stress.shp and outline5.shp
                            (the ICESHEET repo's Greenland_final/shear_stress/qgis)
  PYICESHEET_FORTRAN        the original Fortran ``icesheet`` executable
"""

from __future__ import annotations

import os

BED = os.environ.get(
    "PYICESHEET_BED",
    "/home/awickert/Downloads/BedMachineGreenland-v6.nc",
)
DATA_DIR = os.environ.get(
    "PYICESHEET_GREENLAND_DIR",
    "/home/awickert/models/icesheet/Greenland_final/shear_stress/qgis",
)
SHEAR_STRESS = os.path.join(DATA_DIR, "shear_stress.shp")
MARGIN = os.path.join(DATA_DIR, "outline5.shp")
FORTRAN_ICESHEET = os.environ.get(
    "PYICESHEET_FORTRAN",
    "/home/awickert/models/icesheet/icesheet",
)
