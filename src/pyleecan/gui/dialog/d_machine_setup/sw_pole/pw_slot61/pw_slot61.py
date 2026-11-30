from pyleecan.gui.dialog.d_machine_setup.sw_pole.pole_page import PolePage
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot61.ui_pw_slot61 import Ui_PWSlot61
from pyleecan.slot.slot_w61 import SlotW61


class PWSlot61(Ui_PWSlot61, PolePage):
    """Page to set the Slot Type 61"""

    slot_type = SlotW61
    fields = ("W0", "W1", "W2", "H0", "H1", "H2", "W3", "H3", "H4")
