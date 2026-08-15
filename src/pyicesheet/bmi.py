"""A CSDMS-style Basic Model Interface (BMI) adapter for pyICESHEET.

pyICESHEET is an *equilibrium* model: there is no time evolution. The BMI is
therefore an "outside-looking-in" wrapper (kept out of the numerical core) with
single-shot semantics: :meth:`initialize` builds the model, :meth:`update` runs
the *entire* reconstruction to its steady state, and the time functions
degenerate (start = end = current = 0). This is a common way to expose a steady
solver through BMI.

This is a BMI-*shaped* adapter (the lifecycle and the ``get_value`` grid access
that couplers need). Full ``bmipy.Bmi`` conformance — every ``get_grid_*`` /
``get_var_*`` method — is a later, mechanical step.

``initialize`` takes the same declarative config as :mod:`pyicesheet.run` (a dict
or a YAML file path) — ``solver`` / ``grid`` / ``inputs`` — so the BMI and the CLI
speak one language and share one (area-averaging) input path. The output grid is
the input field grid; the grid solver is raster-native, so there is no
sample-cloud-to-raster resampling step.
"""

from __future__ import annotations

import numpy as np

from .run import build_model

__all__ = ["IceSheetBMI"]

_OUTPUT_VARS = ("land_ice_surface__elevation", "land_ice__thickness")
_VAR_TO_ATTR = {
    "land_ice_surface__elevation": "surface",
    "land_ice__thickness": "thickness",
}
_VAR_UNITS = {
    "land_ice_surface__elevation": "m",
    "land_ice__thickness": "m",
}


class IceSheetBMI:
    """Equilibrium (single-shot) BMI wrapper around :class:`GridModel`."""

    def __init__(self):
        self._model = None
        self._surface = None
        self._resolution = None
        self._done = False

    # -- lifecycle ------------------------------------------------------- #

    def initialize(self, config):
        """Build the model from a run config (dict or YAML file path)."""
        self._model, self._resolution, _ = build_model(config)
        self._done = False

    def update(self):
        """Run the full equilibrium reconstruction (there is only one step)."""
        if self._model is None:
            raise RuntimeError("initialize() must be called before update()")
        self._surface = self._model.solve()
        self._done = True

    def update_until(self, then):
        """Equilibrium model: any target time resolves to the single solve."""
        if not self._done:
            self.update()

    def finalize(self):
        self._model = None
        self._surface = None
        self._grids = {}

    # -- identity / vars ------------------------------------------------- #

    def get_component_name(self):
        return "pyICESHEET (equilibrium perfectly-plastic ice sheet)"

    def get_input_var_names(self):
        return ()

    def get_output_var_names(self):
        return _OUTPUT_VARS

    def get_var_units(self, name):
        return _VAR_UNITS[name]

    def get_var_type(self, name):
        return "float64"

    def get_var_grid(self, name):
        return 0

    # -- time (degenerate: equilibrium) ---------------------------------- #

    def get_start_time(self):
        return 0.0

    def get_end_time(self):
        return 0.0

    def get_current_time(self):
        return 0.0

    def get_time_step(self):
        return 0.0

    def get_time_units(self):
        return "1"

    # -- values / grid --------------------------------------------------- #

    def get_value(self, name):
        """Return the named output as a flattened gridded array."""
        return self._array(name).ravel()

    def get_value_ptr(self, name):
        return self._array(name)

    def get_grid_shape(self, grid=0):
        return self._array("land_ice__thickness").shape

    def get_grid_spacing(self, grid=0):
        return (self._resolution, self._resolution)

    def get_grid_type(self, grid=0):
        return "uniform_rectilinear"

    def get_grid_rank(self, grid=0):
        return 2

    # -- internals ------------------------------------------------------- #

    def _array(self, name):
        """The named output as a 2-D array (the solver's native grid)."""
        if self._surface is None:
            raise RuntimeError("update() must be called before reading values")
        return np.asarray(getattr(self._surface, _VAR_TO_ATTR[name]), dtype=float)
