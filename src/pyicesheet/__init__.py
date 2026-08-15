"""pyICESHEET: equilibrium perfectly-plastic ice-sheet surface reconstruction.

A Pythonic, GIS-enabled port of Evan J. Gowan's ICESHEET. Given a mapped ice
margin, a basal shear-stress field, and bed topography, pyICESHEET reconstructs
the steady-state ice-surface elevation from the perfectly-plastic stress balance.

See ``docs/`` for the design notes describing the physics and architecture.
"""

from . import constants
from . import physics
from .config import ModelConfig, GridConfig, FlowlineConfig
from .fields import RasterField
from .margin import IceMargin
from .flowline import FlowlineIntegrator
from .contour import Contour, ContourManager
from .surface import IceSurface
from .solver import FlowlineModel
from .grid import GridSurface, GridModel, solve_surface_grid
from .tau import tau_from_classes
from . import calibrate
from .run import run, load_config, build_model

__all__ = [
    "constants",
    "physics",
    "ModelConfig",
    "GridConfig",
    "FlowlineConfig",
    "RasterField",
    "IceMargin",
    "FlowlineIntegrator",
    "Contour",
    "ContourManager",
    "IceSurface",
    "GridModel",
    "FlowlineModel",
    "GridSurface",
    "solve_surface_grid",
    "tau_from_classes",
    "calibrate",
    "run",
    "load_config",
    "build_model",
    "__version__",
]

__version__ = "0.0.1.dev0"
