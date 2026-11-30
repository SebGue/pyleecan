from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import KeyPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot10.ui_pm_slot10 import Ui_PMSlot10
from pyleecan.slot.slot_m10 import SlotM10


class PMSlot10(Ui_PMSlot10, KeyPage):
    """Page to set the Slot Magnet Type 10"""

    # Information for Slot combobox
    slot_name = "Rectangular Magnet"
    notch_name = "Rectangular"
    slot_type = SlotM10
    fields = ("W0", "W1", "H0", "H1")
    image = "SlotM10_mag_int_rotor"
    notch_image = "SlotM10_empty"
    key_image = "SlotM10_key"
