from pyleecan.gui.dialog.d_machine_setup.dav_duct.p_vent_trap.ui_p_vent_trap import Ui_PVentTrap
from pyleecan.gui.dialog.d_machine_setup.dav_duct.vent_page import VentPage
from pyleecan.slot.ventilation_trap import VentilationTrap


class PVentTrap(Ui_PVentTrap, VentPage):
    """Page to setup the Ventilation Trap"""

    # Information for Hole combobox
    hole_name = "Trapeze"
    hole_type = VentilationTrap
    fields = ("H0", "D0", "W1", "W2")
