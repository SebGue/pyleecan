"""Page to set the Slot Type 30."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot30.ui_pw_slot30 import Ui_PWSlot30
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w30 import SlotW30


class PWSlot30(Ui_PWSlot30, SlotPage):
    """Page to set the Slot Type 30."""

    # Information for Slot combobox
    slot_name = "Slot Type 30"
    """Name of the slot in the combobox"""
    slot_type = SlotW30
    """Slot class of the page"""
    fields = ("W0", "W3", "H0", "H1", "R1", "R2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW30_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW30_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
