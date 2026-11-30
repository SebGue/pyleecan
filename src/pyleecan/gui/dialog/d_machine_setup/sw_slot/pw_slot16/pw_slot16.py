from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot16.ui_pw_slot16 import Ui_PWSlot16
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w16 import SlotW16


class PWSlot16(Ui_PWSlot16, SlotPage):
    """Page to set the Slot Type 16"""

    # Information for Slot combobox
    slot_name = "Slot Type 16"
    slot_type = SlotW16
    fields = ("W0", "W3", "H0", "H2", "R1")
    image = "SlotW16_wind_int_stator"
    wedge_image = "SlotW16_wedge_full_int_stator"
