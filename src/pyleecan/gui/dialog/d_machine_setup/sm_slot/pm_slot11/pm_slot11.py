from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sm_slot.mag_page import KeyPage
from pyleecan.gui.dialog.d_machine_setup.sm_slot.pm_slot11.ui_pm_slot11 import (
    Ui_PMSlot11,
)
from pyleecan.slot.slot_m11 import SlotM11


class PMSlot11(Ui_PMSlot11, KeyPage):
    """Page to set the Slot Magnet Type 11."""

    # Information for Slot combobox
    slot_name = "Polar Magnet"
    """Name of the slot in the combobox"""
    notch_name = "Polar"
    """Name for the combobox of the notches (None: not a notch)"""
    slot_type = SlotM11
    """Slot class of the page"""
    fields = ("W0", "W1", "H0", "H1")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"W0": ("rad", "deg"), "W1": ("rad", "deg")}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
    image = "SlotM11_mag_int_rotor"
    """Schematics (None: the one of the .ui file)"""
    notch_image = "SlotM11_empty"
    """Schematics of the notch, without _int_rotor or _ext_stator"""
    key_image = "SlotM11_key"
    """Schematics of the notch with a key, without _int_rotor or _ext_stator"""
