"""Page to setup the Ventilation Circ."""

from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_circ.ui_p_vent_circ import Ui_PVentCirc
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.slot.ventilation_circ import VentilationCirc


class PVentCirc(Ui_PVentCirc, VentPage):
    """Page to setup the Ventilation Circ."""

    # Information for Hole combobox
    hole_name = "Circular"
    """Name of the hole in the combobox"""
    hole_type = VentilationCirc
    """Hole class of the page"""
    fields = ("H0", "D0")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
