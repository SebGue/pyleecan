from typing import ClassVar

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot21.ui_pw_slot21 import (
    Ui_PWSlot21,
)
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import H1_UNITS, SlotPage
from pyleecan.slot.slot_w21 import SlotW21


class PWSlot21(Ui_PWSlot21, SlotPage):
    """Page to set the Slot Type 21."""

    # Information for Slot combobox
    slot_name = "Slot Type 21"
    """Name of the slot in the combobox"""
    slot_type = SlotW21
    """Slot class of the page"""
    fields = ("W0", "W1", "W2", "H0", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    unit_combos: ClassVar[dict[str, tuple[str, ...]]] = {"H1": H1_UNITS}
    """Units of the fields having a combobox to choose it (widget c_X_unit)"""
    image = "SlotW21_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW21_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
