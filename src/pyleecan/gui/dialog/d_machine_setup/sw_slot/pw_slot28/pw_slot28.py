"""Page to set the Slot Type 28."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot28.ui_pw_slot28 import Ui_PWSlot28
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w28 import SlotW28


class PWSlot28(Ui_PWSlot28, SlotPage):
    """Page to set the Slot Type 28."""

    # Information for Slot combobox
    slot_name = "Slot Type 28"
    """Name of the slot in the combobox"""
    slot_type = SlotW28
    """Slot class of the page"""
    fields = ("W0", "W3", "R1", "H0", "H3")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW28_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW28_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
