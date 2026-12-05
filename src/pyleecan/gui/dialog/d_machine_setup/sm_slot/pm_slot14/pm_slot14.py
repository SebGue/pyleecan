"""Page to set the Slot Magnet Type 14."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot14.ui_pm_slot14 import Ui_PMSlot14
from pyleecan.slot.slot_m14 import SlotM14


class PMSlot14(Ui_PMSlot14, MagPage):
    """Page to set the Slot Magnet Type 14."""

    # Information for Slot combobox
    slot_name = "Polar Magnet with curved top"
    """Name of the slot in the combobox"""
    slot_type = SlotM14
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1", "Rtopm")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
