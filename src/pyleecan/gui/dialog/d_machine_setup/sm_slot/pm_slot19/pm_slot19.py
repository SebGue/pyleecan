from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot19.ui_pm_slot19 import Ui_PMSlot19
from pyleecan.slot.slot_m19 import SlotM19


class PMSlot19(Ui_PMSlot19, MagPage):
    """Page to set the Slot Magnet Type 19"""

    # Information for Slot combobox
    slot_name = "Trapezoidal Magnet with polar top"
    notch_name = "Trapezoidal"
    slot_type = SlotM19
    fields = ("W0", "W1", "H0")
    image = "SlotM19_mag_int_rotor"
    notch_image = "SlotM19_empty"
