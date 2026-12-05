"""Page to set the Slot Type 62."""

from pyleecan.gui.dialog.d_machine_setup.sw_pole.pole_page import PolePage
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot62.ui_pw_slot62 import Ui_PWSlot62
from pyleecan.slot.slot_w62 import SlotW62


class PWSlot62(Ui_PWSlot62, PolePage):
    """Page to set the Slot Type 62."""

    slot_type = SlotW62
    """Slot class of the page"""
    fields = ("W0", "W1", "W2", "H0", "H1", "H2", "W3", "H3")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
