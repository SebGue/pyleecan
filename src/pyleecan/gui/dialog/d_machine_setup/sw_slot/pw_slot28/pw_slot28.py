from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot28.ui_pw_slot28 import Ui_PWSlot28
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w28 import SlotW28


class PWSlot28(Ui_PWSlot28, SlotPage):
    """Page to set the Slot Type 28"""

    # Information for Slot combobox
    slot_name = "Slot Type 28"
    slot_type = SlotW28
    fields = ("W0", "W3", "R1", "H0", "H3")
    image = "SlotW28_wind_ext_stator"
    wedge_image = "SlotW28_wedge_full_ext_stator"
