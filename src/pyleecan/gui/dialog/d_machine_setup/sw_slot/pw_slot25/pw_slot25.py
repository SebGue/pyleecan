from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot25.ui_pw_slot25 import Ui_PWSlot25
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w25 import SlotW25


class PWSlot25(Ui_PWSlot25, SlotPage):
    """Page to set the Slot Type 25"""

    # Information for Slot combobox
    slot_name = "Slot Type 25"
    slot_type = SlotW25
    fields = ("W3", "W4", "H1", "H2")
    image = "SlotW25_wind_ext_stator"
    wedge_image = "SlotW25_wedge_full_ext_stator"
