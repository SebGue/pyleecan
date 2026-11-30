from pyleecan.gui.dialog.d_machine_setup.sw_pole.pole_page import PolePage
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot60.ui_pw_slot60 import Ui_PWSlot60
from pyleecan.slot.slot_w60 import SlotW60


class PWSlot60(Ui_PWSlot60, PolePage):
    """Page to set the Slot Type 60"""

    slot_type = SlotW60
    fields = ("R1", "W1", "W2", "H1", "H2", "W3", "H3", "H4")
