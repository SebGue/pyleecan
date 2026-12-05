"""Page to set the Slot Type 25."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot25.ui_pw_slot25 import Ui_PWSlot25
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w25 import SlotW25


class PWSlot25(Ui_PWSlot25, SlotPage):
    """Page to set the Slot Type 25."""

    # Information for Slot combobox
    slot_name = "Slot Type 25"
    """Name of the slot in the combobox"""
    slot_type = SlotW25
    """Slot class of the page"""
    fields = ("W3", "W4", "H1", "H2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW25_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW25_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
