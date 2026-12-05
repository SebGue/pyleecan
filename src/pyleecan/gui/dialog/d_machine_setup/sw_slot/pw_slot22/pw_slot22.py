from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot22.ui_pw_slot22 import (
    Ui_PWSlot22,
)
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w22 import SlotW22


class PWSlot22(Ui_PWSlot22, SlotPage):
    """Page to set the Slot Type 22."""

    # Information for Slot combobox
    slot_name = "Slot Type 22"
    """Name of the slot in the combobox"""
    slot_type = SlotW22
    """Slot class of the page"""
    fields = ("W0", "W2", "H0", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"W0": ("rad", "deg"), "W2": ("rad", "deg")}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
    image = "SlotW22_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW22_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
