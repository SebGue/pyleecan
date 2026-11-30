from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot18.ui_pm_slot18 import Ui_PMSlot18
from pyleecan.slot.slot_m18 import SlotM18


class PMSlot18(Ui_PMSlot18, MagPage):
    """Page to set the Slot Magnet Type 18"""

    # Information for Slot combobox
    slot_name = "Ring Magnet"
    slot_type = SlotM18
    fields = ("H0",)
    is_yoke = False
