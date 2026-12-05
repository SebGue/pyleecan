"""Page to set the Slot Type 15."""

from pyleecan.gui.dialog.d_machine_setup.sw_slot.pw_slot15.ui_pw_slot15 import Ui_PWSlot15
from pyleecan.gui.dialog.d_machine_setup.sw_slot.slot_page import SlotPage
from pyleecan.slot.slot_w15 import SlotW15


class PWSlot15(Ui_PWSlot15, SlotPage):
    """Page to set the Slot Type 15."""

    # Information for Slot combobox
    slot_name = "Slot Type 15"
    """Name of the slot in the combobox"""
    slot_type = SlotW15
    """Slot class of the page"""
    fields = ("W0", "W3", "H0", "H1", "H2", "R1", "R2")
    """Fields set by the page (widgets lf_X, in_X, unit_X of the .ui file)"""
    image = "SlotW15_wind_ext_stator"
    """Schematics (None: the one of the .ui file)"""
    wedge_image = "SlotW15_wedge_full_ext_stator"
    """Schematics of the slot with a wedge (None: no wedge)"""
