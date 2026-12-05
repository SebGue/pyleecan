"""Page to set the Slot Magnet Type 13."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot13.ui_pm_slot13 import Ui_PMSlot13
from pyleecan.slot.slot_m13 import SlotM13


class PMSlot13(Ui_PMSlot13, MagPage):
    """Page to set the Slot Magnet Type 13."""

    # Information for Slot combobox
    slot_name = "Rectangular Magnet with curved top"
    """Name of the slot in the combobox"""
    slot_type = SlotM13
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1", "Rtopm")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
