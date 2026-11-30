from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot11.ui_pw_slot11 import Ui_PWSlot11
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, ToothPage
from pyleecan.slot.slot_w11 import SlotW11


class PWSlot11(Ui_PWSlot11, ToothPage):
    """Page to set the Slot Type 11"""

    # Information for Slot combobox
    slot_name = "Slot Type 11"
    slot_type = SlotW11
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2", "R1")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW11_wind_ext_stator"
    wedge_image = "SlotW11_wedge_full_ext_stator"
    cst_tooth_image = "SlotW11_wind_ext_stator_constant_tooth"
    cst_tooth_wedge_image = "SlotW11_wedge_full_ext_stator_constant_tooth"
