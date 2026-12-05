from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sw_pole.pole_page import PolePage
from pyleecan.gui.dialog.d_machine_setup.sw_pole.pw_slot63.ui_pw_slot63 import (
    Ui_PWSlot63,
)
from pyleecan.slot.slot_w63 import SlotW63


class PWSlot63(Ui_PWSlot63, PolePage):
    """Page to set the Slot Type 63."""

    slot_type = SlotW63
    """Slot class of the page"""
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"H1": ("rad", "deg")}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
