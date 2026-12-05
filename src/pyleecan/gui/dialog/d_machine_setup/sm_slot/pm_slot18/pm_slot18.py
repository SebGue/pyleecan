"""Page to set the Slot Magnet Type 18."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot18.ui_pm_slot18 import Ui_PMSlot18
from pyleecan.slot.slot_m18 import SlotM18


class PMSlot18(Ui_PMSlot18, MagPage):
    """Page to set the Slot Magnet Type 18."""

    # Information for Slot combobox
    slot_name = "Ring Magnet"
    """Name of the slot in the combobox"""
    slot_type = SlotM18
    """Slot class of the page"""
    fields = ("H0",)
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    is_yoke = False
    """False if the lamination can have no yoke (magnet only)"""
