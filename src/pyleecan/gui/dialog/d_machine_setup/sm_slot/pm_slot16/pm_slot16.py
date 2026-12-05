"""Page to set the Slot Magnet Type 16."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot16.ui_pm_slot16 import Ui_PMSlot16
from pyleecan.slot.slot_m16 import SlotM16


class PMSlot16(Ui_PMSlot16, MagPage):
    """Page to set the Slot Magnet Type 16."""

    # Information for Slot combobox
    slot_name = "Spoke Rectangular Magnet"
    """Name of the slot in the combobox"""
    slot_type = SlotM16
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
