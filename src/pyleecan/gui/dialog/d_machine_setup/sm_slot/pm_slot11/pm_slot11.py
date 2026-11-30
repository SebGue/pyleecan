from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import KeyPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot11.ui_pm_slot11 import Ui_PMSlot11
from pyleecan.slot.slot_m11 import SlotM11


class PMSlot11(Ui_PMSlot11, KeyPage):
    """Page to set the Slot Magnet Type 11"""

    # Information for Slot combobox
    slot_name = "Polar Magnet"
    notch_name = "Polar"
    slot_type = SlotM11
    fields = ("W0", "W1", "H0", "H1")
    unit_combos = {"W0": ("rad", "deg"), "W1": ("rad", "deg")}
    image = "SlotM11_mag_int_rotor"
    notch_image = "SlotM11_empty"
    key_image = "SlotM11_key"
