from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot30.ui_pw_slot30 import Ui_PWSlot30
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w30 import SlotW30


class PWSlot30(Ui_PWSlot30, SlotPage):
    """Page to set the Slot Type 30"""

    # Information for Slot combobox
    slot_name = "Slot Type 30"
    slot_type = SlotW30
    fields = ("W0", "W3", "H0", "H1", "R1", "R2")
    image = "SlotW30_wind_ext_stator"
    wedge_image = "SlotW30_wedge_full_ext_stator"
