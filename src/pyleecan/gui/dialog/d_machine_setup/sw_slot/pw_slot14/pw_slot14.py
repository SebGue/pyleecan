from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot14.ui_pw_slot14 import (
    Ui_PWSlot14,
)
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import (
    H1_UNITS,
    WedgeTypePage,
)
from pyleecan.slot.slot_w14 import SlotW14


class PWSlot14(Ui_PWSlot14, WedgeTypePage):
    """Page to set the Slot Type 14."""

    # Information for Slot combobox
    slot_name = "Slot Type 14"
    """Name of the slot in the combobox"""
    slot_type = SlotW14
    """Slot class of the page"""
    fields = ("W0", "W3", "H0", "H1", "H3")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"H1": H1_UNITS}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
    image = "SlotW14_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW14_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
    wedge_type_image = "SlotW14_wedge_type_1_ext_stator"
    """Schematics with the wedge of type 1"""
