from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot15.ui_pw_slot15 import Ui_PWSlot15
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w15 import SlotW15


class PWSlot15(Ui_PWSlot15, SlotPage):
    """Page to set the Slot Type 15"""

    # Information for Slot combobox
    slot_name = "Slot Type 15"
    slot_type = SlotW15
    fields = ("W0", "W3", "H0", "H1", "H2", "R1", "R2")
    image = "SlotW15_wind_ext_stator"
    wedge_image = "SlotW15_wedge_full_ext_stator"
