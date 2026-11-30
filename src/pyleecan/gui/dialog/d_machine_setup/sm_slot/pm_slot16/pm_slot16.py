from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot16.ui_pm_slot16 import Ui_PMSlot16
from pyleecan.slot.slot_m16 import SlotM16


class PMSlot16(Ui_PMSlot16, MagPage):
    """Page to set the Slot Magnet Type 16"""

    # Information for Slot combobox
    slot_name = "Spoke Rectangular Magnet"
    slot_type = SlotM16
    fields = ("W0", "W1", "H0", "H1")
