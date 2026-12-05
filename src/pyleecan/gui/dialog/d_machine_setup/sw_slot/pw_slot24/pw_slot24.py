"""Page to set the Slot Type 24."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot24.ui_pw_slot24 import Ui_PWSlot24
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w24 import SlotW24


class PWSlot24(Ui_PWSlot24, SlotPage):
    """Page to set the Slot Type 24."""

    # Information for Slot combobox
    slot_name = "Slot Type 24"
    """Name of the slot in the combobox"""
    slot_type = SlotW24
    """Slot class of the page"""
    fields = ("W3", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
