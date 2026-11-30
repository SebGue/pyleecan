from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_polar.ui_p_vent_polar import Ui_PVentPolar
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.slot.ventilation_polar import VentilationPolar


class PVentPolar(Ui_PVentPolar, VentPage):
    """Page to setup the Ventilation Polar"""

    # Information for Hole combobox
    hole_name = "Polar"
    hole_type = VentilationPolar
    fields = ("H0", "D0", "W1")
    unit_combos = {"W1": ("rad", "deg")}
