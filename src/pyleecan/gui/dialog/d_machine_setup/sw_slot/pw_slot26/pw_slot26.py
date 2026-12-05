"""Page to set the Slot Type 26."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot26.ui_pw_slot26 import Ui_PWSlot26
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w26 import SlotW26


class PWSlot26(Ui_PWSlot26, SlotPage):
    """Page to set the Slot Type 26."""

    # Information for Slot combobox
    slot_name = "Slot Type 26"
    """Name of the slot in the combobox"""
    slot_type = SlotW26
    """Slot class of the page"""
    fields = ("W0", "H0", "H1", "R1", "R2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW26_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW26_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
