"""Page to set the Slot Magnet Type 19."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import MagPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot19.ui_pm_slot19 import Ui_PMSlot19
from pyleecan.slot.slot_m19 import SlotM19


class PMSlot19(Ui_PMSlot19, MagPage):
    """Page to set the Slot Magnet Type 19."""

    # Information for Slot combobox
    slot_name = "Trapezoidal Magnet with polar top"
    """Name of the slot in the combobox"""
    notch_name = "Trapezoidal"
    """Name for the combobox of the notches (None: not a notch)"""
    slot_type = SlotM19
    """Slot class of the page"""
    fields = ("W0", "W1", "H0")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotM19_mag_int_rotor"
    """Schematics (None: the one of the .ui file)"""
    notch_image = "SlotM19_empty"
    """Schematics of the notch, without _int_rotor or _ext_stator"""
