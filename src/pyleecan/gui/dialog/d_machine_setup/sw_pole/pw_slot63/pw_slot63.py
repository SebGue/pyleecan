from pyleecan.gui.dialog.d_machine_setup.sw_pole.pole_page import PolePage
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot63.ui_pw_slot63 import Ui_PWSlot63
from pyleecan.slot.slot_w63 import SlotW63


class PWSlot63(Ui_PWSlot63, PolePage):
    """Page to set the Slot Type 63"""

    slot_type = SlotW63
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    unit_combos = {"H1": ("rad", "deg")}
