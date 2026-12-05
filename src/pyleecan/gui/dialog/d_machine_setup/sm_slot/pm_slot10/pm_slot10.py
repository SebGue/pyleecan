"""Page to set the Slot Magnet Type 10."""

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import KeyPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot10.ui_pm_slot10 import Ui_PMSlot10
from pyleecan.slot.slot_m10 import SlotM10


class PMSlot10(Ui_PMSlot10, KeyPage):
    """Page to set the Slot Magnet Type 10."""

    # Information for Slot combobox
    slot_name = "Rectangular Magnet"
    """Name of the slot in the combobox"""
    notch_name = "Rectangular"
    """Name for the combobox of the notches (None: not a notch)"""
    slot_type = SlotM10
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotM10_mag_int_rotor"
    """Schematics (None: the one of the .ui file)"""
    notch_image = "SlotM10_empty"
    """Schematics of the notch, without _int_rotor or _ext_stator"""
    key_image = "SlotM10_key"
    """Schematics of the notch with a key, without _int_rotor or _ext_stator"""
