from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot23.ui_pw_slot23 import Ui_PWSlot23
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, ToothPage
from pyleecan.slot.slot_w23 import SlotW23


class PWSlot23(Ui_PWSlot23, ToothPage):
    """Page to set the Slot Type 23"""

    # Information for Slot combobox
    slot_name = "Slot Type 23"
    slot_type = SlotW23
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW23_wind_ext_stator"
    wedge_image = "SlotW23_wedge_full_ext_stator"
    cst_tooth_image = "SlotW23_wind_ext_stator_constant_tooth"
    cst_tooth_wedge_image = "SlotW23_wedge_full_ext_stator_constant_tooth"
