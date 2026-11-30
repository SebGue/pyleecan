from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot14.ui_pw_slot14 import Ui_PWSlot14
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, WedgeTypePage
from pyleecan.slot.slot_w14 import SlotW14


class PWSlot14(Ui_PWSlot14, WedgeTypePage):
    """Page to set the Slot Type 14"""

    # Information for Slot combobox
    slot_name = "Slot Type 14"
    slot_type = SlotW14
    fields = ("W0", "W3", "H0", "H1", "H3")
    unit_combos = {"H1": H1_UNITS}
    image = "SlotW14_wind_ext_stator"
    wedge_image = "SlotW14_wedge_full_ext_stator"
    wedge_type_image = "SlotW14_wedge_type_1_ext_stator"
