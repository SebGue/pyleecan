"""Tests of the GUI: units in meters; ``incomplete`` (``incomplete_object``) for the tests of the pages."""

import sys

from pyleecan._core.incomplete import incomplete_object as incomplete
from pyleecan.gui import gui_option

__all__ = ["incomplete"]

gui_option.unit.unit_m = 0  # Select m as unit
gui_option.unit.unit_m2 = 0  # Select m² as unit

# Disable GUI log
sys.stdout = sys.__stdout__
sys.stderr = sys.__stderr__
