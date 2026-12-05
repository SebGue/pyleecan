"""Page to set the Slot Magnet Type 12."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot12.ui_pm_slot12 import Ui_PMSlot12
from pyleecan.slot.slot_m12 import SlotM12


class PMSlot12(Ui_PMSlot12, MagPage):
    """Page to set the Slot Magnet Type 12."""

    # Information for Slot combobox
    slot_name = "Rectangular Magnet with polar top"
    """Name of the slot in the combobox"""
    slot_type = SlotM12
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
