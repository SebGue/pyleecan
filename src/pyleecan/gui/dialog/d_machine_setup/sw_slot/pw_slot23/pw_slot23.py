from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot23.ui_pw_slot23 import (
    Ui_PWSlot23,
)
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, ToothPage
from pyleecan.slot.slot_w23 import SlotW23


class PWSlot23(Ui_PWSlot23, ToothPage):
    """Page to set the Slot Type 23."""

    # Information for Slot combobox
    slot_name = "Slot Type 23"
    """Name of the slot in the combobox"""
    slot_type = SlotW23
    """Slot class of the page"""
    fields = ("W0", "W1", "W2", "W3", "H0", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"H1": H1_UNITS}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
    image = "SlotW23_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW23_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
    cst_tooth_image = "SlotW23_wind_ext_stator_constant_tooth"
    """Schematics of the slot with a constant tooth width"""
    cst_tooth_wedge_image = "SlotW23_wedge_full_ext_stator_constant_tooth"
    """Schematics of the slot with a constant tooth width and a wedge"""
