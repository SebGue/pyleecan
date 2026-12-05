from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_polar.ui_p_vent_polar import (
    Ui_PVentPolar,
)
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.slot.ventilation_polar import VentilationPolar


class PVentPolar(Ui_PVentPolar, VentPage):
    """Page to setup the Ventilation Polar."""

    # Information for Hole combobox
    hole_name = "Polar"
    """Name of the hole in the combobox"""
    hole_type = VentilationPolar
    """Hole class of the page"""
    fields = ("H0", "D0", "W1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"W1": ("rad", "deg")}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
