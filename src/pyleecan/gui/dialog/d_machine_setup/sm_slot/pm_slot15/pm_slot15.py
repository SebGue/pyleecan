from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot15.ui_pm_slot15 import Ui_PMSlot15
from pyleecan.slot.slot_m15 import SlotM15


class PMSlot15(Ui_PMSlot15, MagPage):
    """Page to set the Slot Magnet Type 15"""

    # Information for Slot combobox
    slot_name = "Polar Magnet with curved top and parallel sides"
    slot_type = SlotM15
    fields = ("W0", "W1", "H0", "H1", "Rtopm")
