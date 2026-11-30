from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_circ.ui_p_vent_circ import Ui_PVentCirc
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.slot.ventilation_circ import VentilationCirc


class PVentCirc(Ui_PVentCirc, VentPage):
    """Page to setup the Ventilation Circ"""

    # Information for Hole combobox
    hole_name = "Circular"
    hole_type = VentilationCirc
    fields = ("H0", "D0")
